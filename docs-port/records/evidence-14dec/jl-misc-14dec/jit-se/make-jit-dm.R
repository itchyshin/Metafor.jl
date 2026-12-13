# R1 test (agreed jitter) for DeltaMethod/vec-zerovar-second and vec-zerovar-ident of lane jl-w2-result-classes (x = c(0.42, -0.17), V = diag(c(0.031, 0))).
suppressMessages({library(metafor); library(jsonlite)}); stopifnot(as.character(packageVersion("metafor")) == "5.3.4")
source("/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/jl-misc-14dec/run/predict-confint/jit_lib.R")
out <- list()
for (s in 0:20) {
  set.seed(s); x <- c(0.42, -0.17); V <- matrix(c(0.031, 0, 0, 0), 2, 2)
  if (s > 0) { x <- jit_num(x, 1e-12); V <- jit_obj(V, 1e-12) }
  a <- deltamethod(x, V, fun = function(x) x[2]); b <- deltamethod(x, V, fun = function(x) c(x[1], x[2]))
  out[[as.character(s)]] <- list(second_zval = as.numeric(a$tab$zval), ident_zval = as.numeric(b$tab$zval), second_se = as.numeric(a$tab$se))
}
writeLines(toJSON(out, auto_unbox = TRUE, digits = I(17), na = "string"), "jit-dm.json")
