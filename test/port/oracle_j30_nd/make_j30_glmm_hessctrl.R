# Oracle for part 5 of test/port/runtests_j30_numderiv.jl: rma.glmm(measure = "OR", model = "CM.EL") on dat.bcg with
# control = list(dnchgcalc = "dnoncenhypergeom", hessianCtrl = ...). hessianCtrl is numDeriv's method.args.
# Run: R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 Rscript make_j30_glmm_hessctrl.R   (from this folder)
suppressMessages(library(metafor))
s17 <- function(v) sprintf("%.17g", v)
cases <- list(
  FE_r4 = list(method = "FE", hc = list(r = 4), needs_patch = FALSE),
  FE_r4_eps_zerotol = list(method = "FE", hc = list(r = 4, eps = 0.05, zero.tol = 1), needs_patch = FALSE),
  ML_r4 = list(method = "ML", hc = list(r = 4), needs_patch = FALSE),
  ML_r4_eps_zerotol = list(method = "ML", hc = list(r = 4, eps = 0.05, zero.tol = 1), needs_patch = TRUE)
)
out <- list(cases = list())
for (id in names(cases)) {
  cs <- cases[[id]]
  fit <- rma.glmm(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = dat.bcg, model = "CM.EL", method = cs$method,
                  control = list(dnchgcalc = "dnoncenhypergeom", hessianCtrl = cs$hc))
  out$cases[[id]] <- list(method = cs$method, hessianCtrl = lapply(cs$hc, s17), needs_patch = cs$needs_patch,
                          beta = s17(c(fit$beta)), se = s17(fit$se), tau2 = s17(fit$tau2))
  cat(id, sprintf("%.10g", fit$se), "\n")
}
out$versions <- list(R = R.version.string, metafor = as.character(packageVersion("metafor")), numDeriv = as.character(packageVersion("numDeriv")))
jsonlite::write_json(out, "oracle-j30-glmm-hessctrl.json", auto_unbox = TRUE, digits = NA)
