# R 4.6.0, metafor 5.3-4 reference for test/port/runtests_sel_trunc_rorder.jl
# Run: R_LIBS_SITE= R_LIBS=<metafor 5.3-4 library> Rscript sel_trunc_rorder_r_22dec.R
options(na.action="na.omit"); library(metafor)
yi <- c(-0.2616,-0.7262,-0.3173,-0.4774,0.0769,-0.4565,0.0168,-0.4853,-0.8126)
vi <- c(0.0512,0.0441,0.0309,0.0933,0.1243,0.0869,0.1235,0.0966,0.0492)
hx <- function(v) paste0("[", paste(sprintf("%a", v), collapse=", "), "]")
cases <- list(list("c00250", yi, vi, "greater", "trunc"),
              list("c00250_neg", -yi, vi, "less", "trunc"))
for (cs in cases) {
  res <- rma(cs[[2]], cs[[3]], method="ML")
  s <- try(selmodel(res, type=cs[[5]], alternative=cs[[4]]), silent=TRUE)
  if (inherits(s, "try-error")) { cat(cs[[1]], "ERROR", s, "\n"); next }
  cat(sprintf("(\"%s\", \"%s\", \"%s\", %s, %s, %s, %s),\n", cs[[1]], cs[[5]], cs[[4]], hx(s$beta), hx(s$tau2), hx(s$delta), hx(s$se)))
}
