# R 4.6.0, metafor 5.3-4 reference for test/port/runtests_glmm_cmel_ml_stall.jl (rma.glmm, model CM.EL, method ML)
# Run: R_LIBS_SITE= R_LIBS=<metafor 5.3-4 library> Rscript glmm_cmel_ml_stall_r_22dec.R
options(na.action="na.omit"); library(metafor)
hx <- function(v) paste0("[", paste(sprintf("%a", v), collapse=", "), "]")
cases <- list(
 list("c00297", c(2,9), c(3,11), c(40,2), c(160,8))
 )
for (cs in cases) {
  res <- try(rma.glmm(ai=cs[[2]], bi=cs[[3]], ci=cs[[4]], di=cs[[5]], measure="OR", model="CM.EL", method="ML"), silent=TRUE)
  if (inherits(res, "try-error")) { cat(cs[[1]], "ERROR", res, "\n"); next }
  cat(sprintf("(\"%s\", %s, %s, %s),\n", cs[[1]], hx(res$beta), hx(res$tau2), hx(res$se)))
}
