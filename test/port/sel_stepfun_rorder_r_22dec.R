# R 4.6.0, metafor 5.3-4 reference for test/port/runtests_sel_stepfun_rorder.jl
options(na.action="na.omit"); library(metafor)
hx <- function(v) paste0("[", paste(sprintf("%a", v), collapse=", "), "]")
cases <- list(
 list("c03220", c(0.6103,0.3637,-0.6205,0.1650,-0.1895,0.2933,-0.1462,0.7855,0.8638,0.1207),
      c(0.1025,0.1329,0.1434,NA,0.1165,0.0412,0.1980,0.1802,0.1673,0.1851), "stepfun", "less", c(0.5,1.0))
 )
for (cs in cases) {
  res <- rma(cs[[2]], cs[[3]], method="ML")
  s <- try(if (is.null(cs[[6]])) selmodel(res, type=cs[[4]], alternative=cs[[5]]) else selmodel(res, type=cs[[4]], alternative=cs[[5]], steps=cs[[6]]), silent=TRUE)
  if (inherits(s, "try-error")) { cat(cs[[1]], "ERROR", s, "\n"); next }
  cat(sprintf("(\"%s\", %s, %s, %s, %s, %s),\n", cs[[1]], hx(s$beta), hx(s$tau2), hx(s$delta), hx(s$se), hx(s$se.delta)))
}
