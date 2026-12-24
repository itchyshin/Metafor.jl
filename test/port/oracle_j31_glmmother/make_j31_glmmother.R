# SPDX-License-Identifier: GPL-2.0-only
# Oracle of test/port/runtests_j31_glmmother.jl (lane jl-glmm-other-13dec): print() of an rma.glmm fit and of its summary
# with digits given at print time, and the digits stored by summary() against a later setmfopt(digits = ).
# Fit: rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, model = "CM.AL") (the port
# matches this fit to 1e-9, so the printed digits test only the digits logic).
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j31_glmmother.R  (from this folder)
suppressPackageStartupMessages(library(metafor))
stopifnot(packageVersion("metafor") == "5.3.4")
library(jsonlite)
out <- list()
cap <- function(expr) capture.output(expr)
gl <- rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, model = "CM.AL")
glm <- rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, mods = ~ ablat, data = dat.bcg, model = "CM.AL")
out$print_default   <- cap(print(gl))
out$print_d2        <- cap(print(gl, digits = 2))
out$print_d5        <- cap(print(gl, digits = 5))
out$print_dnamed    <- cap(print(gl, digits = c(est = 2, var = 5)))
out$print_mods_d3   <- cap(print(glm, digits = 3))
s <- summary(gl)
out$summary_default <- cap(print(s))
out$summary_d2      <- cap(print(s, digits = 2))
# digits stored by summary() win over a later setmfopt(digits = ) (print.summary.rma: digits = x$digits, dmiss = FALSE)
setmfopt(digits = 2)
out$summary_stored_vs_mfopt <- cap(print(s))
out$print_mfopt2    <- cap(print(gl))
out$summary_after_mfopt2 <- cap(print(summary(gl)))
setmfopt(digits = NULL)
out$meta <- list(metafor = as.character(packageVersion("metafor")), R = R.version.string)
writeLines(toJSON(out, auto_unbox = FALSE, pretty = TRUE, digits = NA), "oracle-j31-glmmother.json")
