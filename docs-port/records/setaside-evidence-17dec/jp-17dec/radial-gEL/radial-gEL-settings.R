# JP lane (17 Dec 2026): R's radial.rma trace for the CM.EL fit of the lane jl-w2-plot-data-thin (case radial/gEL: dat.bcg, OR, CM.EL, ML, no moderators)
# under R's default Hessian (numDeriv r = 16) and under R's own other settings (hessianCtrl r = 4; hesspack pracma). Same traced-plot harness as the lane.
# R 4.6.0, metafor 5.3-4 (R_LIBS=Rlib-5.3-4). Read-only use of the lane's trace-lib.R (sha256 in SHA256SUMS of the lane).
Sys.setenv(ORACLE_LIB = Sys.getenv("R_LIBS"))
LANE <- "/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/julia-merge-c-16dec/rerun/lanes/plotdata"
source(file.path(LANE, "trace-lib.R")); E <- mk_env()
b <- dat.bcg
d <- data.frame(ai = as.numeric(b$tpos), bi = as.numeric(b$tneg), ci = as.numeric(b$cpos), di = as.numeric(b$cneg), slab = paste0("T", b$trial))
cret <- function(v) if (is.null(v)) NULL else conv(v)
out <- list(); cases <- list()
for (s in c("default", "r4", "pracma")) {
  ctl <- switch(s, default = list(), r4 = list(hessianCtrl = list(r = 4)), pracma = list(hesspack = "pracma"))
  f <- suppressWarnings(rma.glmm(measure = "OR", ai = ai, bi = bi, ci = ci, di = di, data = d, model = "CM.EL", slab = slab, control = ctl))
  r <- run_traced(E, "radial.rma", f)
  cases[[length(cases) + 1]] <- list(id = paste0("radial/gEL@", s), record = "radial", rfn = "radial.rma", kind = "B", trace = r$trace, ret = cret(r$ret),
                                     extra = list(beta = unname(f$beta), se = f$se, tau2 = f$tau2, ci.lb = f$ci.lb, ci.ub = f$ci.ub))
  cat(sprintf("%-8s beta %.15g se %.12g tau2 %.15g ci %.12g %.12g (%d calls)\n", s, f$beta, f$se, f$tau2, f$ci.lb, f$ci.ub, length(r$trace)))
}
writeLines(jsonlite::toJSON(list(meta = list(R = R.version.string, metafor = as.character(packageVersion("metafor"))), cases = cases), digits = I(17), auto_unbox = TRUE, na = "string", null = "null"), "radial-gEL-settings.json")
